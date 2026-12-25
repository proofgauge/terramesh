"""One W6 signed field with analytic cap, engineering hard diagnostic preview gate."""
from pathlib import Path
import sys,hashlib,json,math,time,resource,ast,heapq,importlib.util
from fractions import Fraction
import numpy as np
T=time.monotonic();OUT=Path(__file__).resolve().parent;BASE=OUT.parent;W4=BASE/'terramesh-w4-nonperiodic-ribbons-private-20261225';W5=BASE/'terramesh-w5-positive-poisson-private-20261225';sys.path.insert(0,str(W5));from poisson_operator import geometry,grid,areas
from field import eval_lobe,overlap_bound,scale_budget
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
checks={OUT/'PLAN.md':'286fe7e6c2e16077a5f4f00cb2cffa08dad821aca14f56115d88c38d7babf398',OUT/'spec.json':'615d5aeaf777b921eac2dea5c8ada874619d1510a869d866b78cddfffa98c5a2',OUT/'field.py':'1eab17c7fa9db8cc79f62af7050c69ffafe20d7321c30947e08958989b5b6a07',OUT/'selftest.py':'6b5ab31da789f68a3a9e1361206e0c313421b973c59439c4ad22b9d7c7e299b7',OUT/'selftest-evidence.json':'33b10bf1d71b9fca92d69543cc55b7cef89cbb081d627805a7bd6dc28ed0087e',W5/'poisson_operator.py':'689646225efb774319af577f1349072c412b03eea01e84c1c8a992fab7e724cb',W5/'training-source.json':'52e24cba6f768094f6faf15d1762390dc0a86d6d61b0ea8171e7e76657e1a7b6',W4/'spec.json':'fa72837fe0d8b780af84a18d0e94f9a2ec3b1d90356637702cb9d8f668d900fa',W4/'probe.py':'1ffad7fe33d0f5207d0319b7eb2c030d1f7dcb0dd60ca6f6be97ffc858aa2d3c'}
for p,h in checks.items():assert sha(p)==h
assert json.loads((OUT/'selftest-evidence.json').read_text())['status']=='PASS_SYNTHETIC_COMPARATOR_PROFILE_BOUNDS_NO_CANDIDATE'
P=json.loads((OUT/'spec.json').read_text());S=json.loads((W4/'spec.json').read_text());K=json.loads((W5/'training-source.json').read_text());N=P['N'];D=P['dx'];M=N*N;L=(N-1)*D;assert P['rms_target_m']==K['training_RMS_median_m'] and P['plane_span_m']==K['training_plane_span_median_m'] and N==65 and D==8000/255.
refs={'local':('terramesh-local-scale-diagnostic-private-20261225/evidence.json','577563e4d3e6d9a44681cadf865128feb79f528b321f38e64bf585da0a1ed0dc'),'pl':('terramesh-source-pl-local-scale-private-20261225/evidence.json','d06ef71ca259f124d08495cdf65a5931cdfeba3d839d481282926e166f639a2f'),'dir':('terramesh-w3-ocn-graph-private-20261225/direction-diagnostic.json','a4008a222f2ce6a13b502722692743c8c8934c5d65f2d98f46d5a561672d3ee7'),'cross':('terramesh-cross-section-statistics-private-20261225/evidence.json','3edc7d8c68ef494d9b8e86a51e259df71dc7b673901a1e89ecd170272d42dcc7'),'spectrum':('terramesh-w4-nonperiodic-ribbons-private-20261225/source-spectral-65.json','19e894b9f9cfb80a09d13afa1c077934f8b311b1dc74bb7d7a67a6b1497b152a'),'metrics_code':('terramesh-judea-dem-reference-private-20261225/metrics.py','07e816c52b593082272401b9332788ea0c7bfdc3c321871cf182a07e4543fb55'),'pl_code':('terramesh-source-pl-local-scale-private-20261225/pl_source.py','edb1270dd510c8490bc1d6604ddf4b4d130e3ab173204ee73757cdebc8581cb5'),'branches_code':('terramesh-drainage-shape-private-20261225/diagnostics.py','ee899d0f38fedc3f3407d05b70ac8d81ddbd9ae4dd0343c44229c8c225310f41'),'cross_code':('terramesh-cross-section-statistics-private-20261225/cross_sections.py','9f260c6e8df05e865323a6e2a044bb19815b94d561208640a0521d2df26e56cb')}
for f,h in refs.values():assert sha(BASE/f)==h
source={k:json.loads((BASE/f).read_text()) for k,(f,h) in refs.items() if not k.endswith('_code')}
xy64,F,boundary=grid(N,D);X=xy64[:,0].reshape(N,N);Y=xy64[:,1].reshape(N,N);geom={};worldadj={};worldweights={}
for k,dt in [('f64',np.float64),('f32',np.float32)]:
 xy=xy64.astype(dt).astype(float);g=geometry(xy,F,N);assert g['pass_geometry'];geom[k]=g;A,w=areas(xy,F);worldweights[k]=w;np.save(OUT/f'xy-{k}.npy',xy.astype(dt),allow_pickle=False)
np.save(OUT/'faces.npy',F,allow_pickle=False)
# Fixed integer generator/draw sequence.
state=P['seed'];mask=(1<<64)-1;draws=0
def rand():
 global state,draws
 state=(state+0x9E3779B97F4A7C15)&mask;z=state;z=((z^(z>>30))*0xBF58476D1CE4E5B9)&mask;z=((z^(z>>27))*0x94D049BB133111EB)&mask;z^=z>>31;draws+=1;return (z>>11)/2**53
ran=lambda u,lr:lr[0]+u*(lr[1]-lr[0]);lobes=[]
for group,signs in [('broad',P['broad_signs']),('secondary',P['secondary_signs'])]:
 for i,sign in enumerate(signs):
  u=[rand() for _ in range(8)];typ=('broad_positive' if sign>0 else 'broad_negative') if group=='broad' else 'secondary';lobes.append(dict(group=group,sign=sign,center=(i+.12+.76*u[0])/len(signs),left_width=ran(u[1],P[typ+'_width']),right_width=ran(u[2],P[typ+'_width']),amplitude=ran(u[3],P[typ+'_amp']),drift=ran(u[4],P['drift']),curve=ran(u[5],P['curve']),start=ran(u[6],P[group+'_start']),duration=ran(u[7],P[group+'_duration'])))
micro=[];i=0
for rlo,rhi in P['micro_rows']:
 for clo,chi in P['micro_cols']:
  r=rlo+math.floor(rand()*(rhi-rlo+1));c=clo+math.floor(rand()*(chi-clo+1));micro.append([r,c,P['micro_amp_m'][i]]);i+=1
assert draws==12*8+12
(OUT/'frozen-draw-table.json').write_text(json.dumps(dict(seed=P['seed'],draw_count=draws,lobes=lobes,micro=micro),indent=2,allow_nan=False)+'\n')
# Actual unit field only, then predeclared amplitude calculation.
th=math.radians(P['theta_deg']);Wv=L*(math.cos(th)+math.sin(th));U=(-math.sin(th)*X+math.cos(th)*Y+L*math.sin(th))/Wv;V=(math.cos(th)*X+math.sin(th)*Y)/Wv
assert min(float(U.min()),float(V.min()))>=-1e-14 and max(float(U.max()),float(V.max()))<=1+1e-14
r=np.zeros((N,N));dv=np.zeros_like(r)
for f in lobes:
 z,dz=eval_lobe(U,V,f);r+=z;dv+=dz/Wv
Kmax,intervals,atU=overlap_bound(lobes,Wv);assert float(dv.min())>=-Kmax-1e-12
budget=scale_budget(r.ravel(),xy64,P['plane_span_m'],Wv,Kmax,P['rms_target_m'],P['relief_range_m'][1],P['derivative_min'],P['max_micro_lowering_m']);np.save(OUT/'unit-signed-R.npy',r,allow_pickle=False);np.save(OUT/'unit-dv-per_m.npy',dv,allow_pickle=False)
base=dict(status='pending',protocol='W6 one diagnostic actual scene, hard engineering/visual eligibility only; all old strict source gates diagnostics and no main',plan_sha256=sha(OUT/'PLAN.md'),spec_sha256=sha(OUT/'spec.json'),probe_sha256=sha(__file__),field_sha256=sha(OUT/'field.py'),setup_sha256=sha(OUT/'selftest-evidence.json'),source_hashes={k:h for k,(f,h) in refs.items()},draw_table_sha256=sha(OUT/'frozen-draw-table.json'),exact_old_gate_source_sha256=sha(W4/'probe.py'),spec=P,geometry=geom,analytic_overlap_bound=dict(K_m_per_m=Kmax,max_bound_U=atU,lobe_intervals=intervals,actual_grid_unit_dv_min=float(dv.min()),actual_grid_unit_dv_max=float(dv.max())),budget=budget,Hraw_generated=False,Hfinal_generated=False,hard_preview_eligible=False,rendered=False,repo_changed=False)
def finish(status,**kw):
 base.update(status=status,**kw,wall_s=time.monotonic()-T,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024);(OUT/'evidence.json').write_text(json.dumps(base,indent=2,allow_nan=False)+'\n');print(json.dumps({k:base[k] for k in ('status','budget','Hraw_generated','Hfinal_generated','hard_preview_eligible','wall_s','peak_rss_mib')},indent=2))
if not budget['pass_budget']:finish('HOLD_ANALYTIC_NO_HRAW_NO_PREVIEW');raise SystemExit(0)
s0=budget['selected_s'];Hraw=P['plane_span_m']*V+s0*r;assert np.all(np.isfinite(Hraw));base['Hraw_generated']=True;actual_der=P['plane_span_m']/Wv+s0*dv;sample_der_ok=bool(float(actual_der.min())>=budget['directional_lower_bound']-1e-12);base['actual_grid_sample_v_derivative']=dict(min=float(actual_der.min()),max=float(actual_der.max()),pass_bound=sample_der_ok)
# Reuse W4 exact source comparator functions only, all original shape gates diagnostic.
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
def hard(stage):
 rows={};good=True
 for k,rr in gate_tables[stage].items():
  val=report[stage][k]['surface']['relief_m'];rlo,rhi=P['relief_range_m'];shape=report[stage][k]['surface']['slope_deg_p10_p50_p90_p99_max'];items=[r for r in rr if r['kind'] in ('storage','geometry')];items=items+[dict(name='new_diagnostic_relief_safety',value=val,lower=rlo,upper=rhi,pass_gate=bool(rlo<=val<=rhi)),dict(name='finite_slope_range',value=shape,pass_gate=bool(all(math.isfinite(s) and 0<=s<90 for s in shape)))];rows[k]=items;good=good and all(r['pass_gate'] for r in items)
 return bool(good),rows
_=eval_field(Hraw,'raw');rawpass,hardraw=hard('raw');rawpass=rawpass and sample_der_ok
base['hard_raw_pass']=rawpass
if not rawpass:finish('HOLD_HRAW_HARD_SAFETY_NO_FINAL_OR_PREVIEW',hard_raw_gate=hardraw,old_gate_tables_diagnostic=gate_tables,metrics=report);raise SystemExit(0)
# One fixed micro lowering independent of field. All real shape tests remain diagnostics.
cut=np.zeros((N,N));cnt=np.zeros((N,N),np.int32);rad=P['micro_radius_grid']*D
for r0,c0,amp in micro:
 z=amp*np.maximum(0.,1.-((X-c0*D)**2+(Y-r0*D)**2)/rad**2)**2;cnt+=(z>0);cut=np.maximum(cut,z)
assert cnt.max()==1 and np.count_nonzero(cnt)<=54 and cut.max()<=.9+1e-15
Hfinal=Hraw-cut;assert np.all(Hfinal<=Hraw);np.save(OUT/'micro-lowering-f64.npy',cut,allow_pickle=False);base['Hfinal_generated']=True
_=eval_field(Hfinal,'final');finalpass,hardfinal=hard('final');ledger={};good=True
for k,dt in [('f64',np.float64),('f32',np.float32)]:
 raw=arrays[('raw',k)];fin=arrays[('final',k)];delta=raw['H']-fin['H'];tol=2*float(np.max(np.spacing(np.abs(raw['H']).astype(dt)).astype(float)));dpass=bool(np.all(delta>=0) and np.max(delta)<=.9+tol);rows={}
 for typ in ('D8','PL','world'):
  fr=raw[typ]['fill'];ff=fin[typ]['fill'];bad=0
  for a,b,c,d in zip(fr,ff,raw['H'],fin['H']):
   aa,bb,cc,dd=map(lambda x:Fraction.from_float(float(x)),(a,b,c,d));bad+=(bb-dd>aa-cc+(cc-dd))
  ok=bool(np.all(ff<=fr) and bad==0);rows[typ]=dict(pf_monotonic=bool(np.all(ff<=fr)),depth_inequality_exact_bad=int(bad),pass_gate=ok);good=good and ok
 ledger[k]=dict(min_delta_m=float(delta.min()),max_delta_m=float(delta.max()),mean_delta_m=float(delta.mean()),dual_area_mean_delta_m=float(np.dot(worldweights[k],delta)/worldweights[k].sum()),lowered_nodes=int(np.count_nonzero(delta>0)),cast_allowance_m=tol,pass_delta=dpass,graph_rows=rows);good=good and dpass;np.save(OUT/f'actual-lowering-{k}.npy',delta,allow_pickle=False)
# Joint descriptive score with calibrated plane/RMS excluded, no preview gate.
keys_macro=['relief_m','r5_m','r16_m'];keys_slope=['slope_med_deg','slope_p90_deg','lap_p10_per_m','lap_p90_per_m'];keys_spectral=['spectral_band_'+str(i) for i in (2,3,4,5,6)];keys_hydro=['D8_density025','D8_density1','PL_source_density025','PL_source_density1','D8_branches025','PL_source_branches025'];blocks={'macro':keys_macro,'slope_curvature':keys_slope,'texture':keys_spectral,'hydro':keys_hydro};kd=sum(blocks.values(),[])
refrows=[];plmap={(v['region'],v['row'],v['col']):v for v in source['pl']['windows']};spmap={(v['region'],v['row'],v['col']):v for v in specsource['window_statistics']}
for reg,g in source['local']['source'].items():
 for key,row in g['aggregate_windows'].items():
  i,j=map(int,key.split(','));q=plmap[(reg,i,j)];sp=spmap[(reg,i,j)];vals={k:row[k] for k in keys_macro+keys_slope};vals.update({nam:sp['bands_m2'][z] for nam,z in zip(keys_spectral,(2,3,4,5,6))});vals.update(D8_density025=row['density025'],D8_density1=row['density1'],PL_source_density025=q['conditioned']['streams']['250000']['density_km_km2'],PL_source_density1=q['conditioned']['streams']['1000000']['density_km_km2'],D8_branches025=row['branches025'],PL_source_branches025=q['conditioned']['streams']['250000']['branches']);refrows.append((reg,i,j,vals))
def transform(key,v):
 if key in keys_macro:return math.log(max(v,1e-8))
 if key.startswith('slope'):return float(v)
 if key.startswith('lap'):return math.asinh(v/.001)
 if key in keys_spectral:return math.log(max(v,1e-8))
 if 'density' in key:return math.log1p(v/.1)
 return math.log1p(v)
train=np.array([[transform(k,v[k]) for k in kd] for reg,i,j,v in refrows if reg=='central']);q25,med,q75=np.quantile(train,[.25,.5,.75],axis=0);scale=np.maximum((q75-q25)/1.349,.10)
def score(v):
 z=np.abs((np.array([transform(k,v[k]) for k in kd])-med)/scale);out={};i=0
 for key,ls in blocks.items():out[key]=float(z[i:i+len(ls)].mean());i+=len(ls)
 return dict(block_scores=out,overall=max(out.values()))
hold=[dict(region=reg,row=i,col=j,**score(v)) for reg,i,j,v in refrows if reg!='central'];assert len(hold)==18 and len(train)==9;threshold=max(q['overall'] for q in hold);candidate_joint={k:score({r['name']:r['value'] for r in rows if r['name'] in kd}) for k,rows in gate_tables['final'].items()}
base['hard_preview_eligible']=bool(finalpass and good)
finish('HARD_PREVIEW_ELIGIBLE_DIAGNOSTIC_ONLY' if finalpass and good else 'HOLD_HARD_SAFETY_NO_PREVIEW',hard_raw_gate=hardraw,hard_final_gate=hardfinal,lowering_ledger=ledger,lowering_ledger_pass=bool(good),micro_support=int(np.count_nonzero(cnt)),micro_mean_m=float(cut.mean()),old_gate_tables_diagnostic=gate_tables,metrics=report,joint_descriptive=dict(training9_prior_seen_holdout18=True,blocks=blocks,transforms='log_macro/asinh_lap/log_psd/log1p_density_and_branches',feature_medians=dict(zip(kd,med.tolist())),feature_scales=dict(zip(kd,scale.tolist())),heldout_scores=hold,holdout_rank18_threshold=threshold,candidate=candidate_joint,not_acceptance_gate=True))
print('HARD FINAL FAILS',json.dumps({k:[r for r in rows if not r['pass_gate']] for k,rows in hardfinal.items()}));print('JOINT',json.dumps(dict(threshold=threshold,candidate=candidate_joint)))
