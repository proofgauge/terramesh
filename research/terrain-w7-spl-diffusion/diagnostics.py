"""W7 terminal read-only metrics on exact C++ paired output. Old51 are diagnostics only."""
from pathlib import Path
import sys,ast,hashlib,json,math,time,resource,heapq,importlib.util
import numpy as np
T=time.monotonic();OUT=Path(__file__).resolve().parent;BASE=OUT.parent;W4=BASE/'terramesh-w4-nonperiodic-ribbons-private-20261225';W5=BASE/'terramesh-w5-positive-poisson-private-20261225';sys.path.insert(0,str(W5));from poisson_operator import grid,geometry,areas
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
checks={OUT/'PLAN.md':'6b6cecae7ee2e3dd334e837e5d7468fd62cefbb704f5e919e9ae40af736438ca',OUT/'spec.json':'ce592e8ee6e2cbfa0b70b8b84a4d6e0e95ec32c2bdc15a3fa29143459e05bcb7',OUT/'probe.cpp':'5d726832ace4bf00e1c3aee1b0017c81eda1eaf594ef00f3cb4641cf896c0fe4',OUT/'probe':'9da5d8cf97dcb458da9b3f0ebc59e27a5c103de9c9f5de4d0946ca14d18752c3',OUT/'synthetic-units.json':'195ffd48ba5c4387ab99675380281f366ee7605263a2fbc7cb0f4018ac1f7773',W4/'probe.py':'1ffad7fe33d0f5207d0319b7eb2c030d1f7dcb0dd60ca6f6be97ffc858aa2d3c',W5/'poisson_operator.py':'689646225efb774319af577f1349072c412b03eea01e84c1c8a992fab7e724cb'}
for p,h in checks.items():assert sha(p)==h
assert json.loads((OUT/'synthetic-units.json').read_text())['synthetic_units_pass'];P=json.loads((OUT/'spec.json').read_text());S=json.loads((W4/'spec.json').read_text());N=P['N'];D=P['dx'];M=N*N;L=(N-1)*D;assert N==65 and D==31.25
run=json.loads((OUT/'run-summary.json').read_text());assert run['status']=='PAIRED_RUN_COMPLETE';steps={}
for k,n in [('coarse',250),('fine',500)]:
 rr=[json.loads(line) for line in (OUT/f'{k}-steps.jsonl').read_text().splitlines()];assert len(rr)==n and rr[-1]['time_yr']==20000 and all(r['step']==i+1 for i,r in enumerate(rr));assert all(r['step_ledger_relative']<=1e-10 and r['cum_ledger_relative']<=1e-10 and r['implicit_residual_m']<=1e-10 and r['virtual_area_relative']<=1e-10 for r in rr);steps[k]=dict(steps=n,sha256=sha(OUT/f'{k}-steps.jsonl'),max_virtual_fill_m=max(r['virtual_fill_max_m'] for r in rr),final_virtual_nonF_edge_fraction=rr[-1]['virtual_non_actual_F_edge_fraction'],max_virtual_nonF_edge_fraction=max(r['virtual_non_actual_F_edge_fraction'] for r in rr),max_ponded=max(r['ponded_identity_nodes'] for r in rr),max_SPL_step_m=max(r['max_SPL_step_m'] for r in rr))
refs={'local':('terramesh-local-scale-diagnostic-private-20261225/evidence.json','577563e4d3e6d9a44681cadf865128feb79f528b321f38e64bf585da0a1ed0dc'),'pl':('terramesh-source-pl-local-scale-private-20261225/evidence.json','d06ef71ca259f124d08495cdf65a5931cdfeba3d839d481282926e166f639a2f'),'dir':('terramesh-w3-ocn-graph-private-20261225/direction-diagnostic.json','a4008a222f2ce6a13b502722692743c8c8934c5d65f2d98f46d5a561672d3ee7'),'cross':('terramesh-cross-section-statistics-private-20261225/evidence.json','3edc7d8c68ef494d9b8e86a51e259df71dc7b673901a1e89ecd170272d42dcc7'),'spectrum':('terramesh-w4-nonperiodic-ribbons-private-20261225/source-spectral-65.json','19e894b9f9cfb80a09d13afa1c077934f8b311b1dc74bb7d7a67a6b1497b152a'),'metrics_code':('terramesh-judea-dem-reference-private-20261225/metrics.py','07e816c52b593082272401b9332788ea0c7bfdc3c321871cf182a07e4543fb55'),'branches_code':('terramesh-drainage-shape-private-20261225/diagnostics.py','ee899d0f38fedc3f3407d05b70ac8d81ddbd9ae4dd0343c44229c8c225310f41'),'cross_code':('terramesh-cross-section-statistics-private-20261225/cross_sections.py','9f260c6e8df05e865323a6e2a044bb19815b94d561208640a0521d2df26e56cb')}
for f,h in refs.values():assert sha(BASE/f)==h
source={k:json.loads((BASE/f).read_text()) for k,(f,h) in refs.items() if not k.endswith('_code')}
xy64,F,boundary=grid(N,D);geom={};worldweights={};worldadj={}
for k,dt in [('f64',np.float64),('f32',np.float32)]:
 xy=xy64.astype(dt).astype(float);g=geometry(xy,F,N);assert g['pass_geometry'];geom[k]=g;A,w=areas(xy,F);worldweights[k]=w;np.save(OUT/f'xy-{k}.npy',xy.astype(dt),allow_pickle=False)
np.save(OUT/'faces.npy',F,allow_pickle=False)
# Original source functions with actual pitch explicitly changed; source evidence unchanged.
def modload(path,name):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
m=modload(BASE/refs['metrics_code'][0],'metrics_fixed');assert m.D==8000/255.;m.D=D
# PL same a-c topology but actual D=31.25; integer incidence-area exact rational threshold.
OFF=((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(1,1));weights=np.bincount(F.ravel(),minlength=M).astype(np.int64);assert weights.sum()==24576
adj=[[] for _ in range(M)]
for i in range(M):
 r,c=divmod(i,N)
 for dr,dc in OFF:
  y,x=r+dr,c+dc
  if 0<=y<N and 0<=x<N:adj[i].append((y*N+x,D*math.hypot(dr,dc),dr,dc))
assert {tuple(sorted((i,int(z[0])))) for i,ls in enumerate(adj) for z in ls}=={tuple(sorted((int(a),int(b)))) for f in F for a,b in zip(f,np.roll(f,1))}
for k,dt in [('f64',np.float64),('f32',np.float32)]:
 xy=xy64.astype(dt).astype(float);worldadj[k]=[[(j,float(np.linalg.norm(xy[i]-xy[j])),dy,dx) for j,l,dy,dx in adj[i]] for i in range(M)]
def route(h):
 r=np.full(M,-1,dtype=np.int64)
 for i in np.flatnonzero(~boundary):
  best=0.
  for j,l,_,_ in adj[i]:
   z=(h[i]-h[j])/l
   if z>best:best=z;r[i]=j
 return r
def flow(h,r,order):
 a=weights.copy();exits=boundary.copy();pos=np.empty(M,np.int64);pos[order]=np.arange(M);ii=np.flatnonzero(r>=0);assert np.all(pos[r[ii]]<pos[ii])
 for i in order:
  if r[i]>=0:exits[i]=exits[r[i]]
 for i in order[::-1]:
  if r[i]>=0:a[r[i]]+=a[i]
 assert a[r<0].sum()==weights.sum();st={}
 for th in (250000,1000000):
  ii=np.flatnonzero((r>=0)&(a*15625>=th*96));dr=r[ii]//N-ii//N;dc=r[ii]%N-ii%N;le=D*np.hypot(dr,dc);total=float(le.sum());deg=np.bincount(r[ii],minlength=M);st[str(th)]=dict(density_km_km2=total*1000/L**2,branches=int(np.count_nonzero(deg>=2)),length_fractions={k:float(le[mask].sum()/total) if total else None for k,mask in [('NS',dc==0),('EW',dr==0),('same_sign_diag',dr*dc>0),('opposite_sign_diag',dr*dc<0)]})
 return dict(outlet_fraction=float(weights[exits].sum()/weights.sum()),stops=int(np.count_nonzero((r<0)&~boundary)),streams=st)
pns=dict(adj=adj,weights=weights,route=route,flow=flow)
def source_fn(path,names,env):
 tree=ast.parse(path.read_text(),filename=str(path));sub=ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names],type_ignores=[]);exec(compile(sub,str(path),'exec'),env);return env
cs=source_fn(BASE/refs['cross_code'][0],{'height','stat'},{'np':np,'m':m});bs=source_fn(BASE/refs['branches_code'][0],{'graph'},{'np':np,'math':math,'m':m,'D':D});loc=source['local']['summary'];ps=source['pl']['summary'];dirs=source['dir']['source_27_windows'];specsource=source['spectrum'];caps=S['storage_D8_upper'];pcaps=S['storage_PL_upper'];win=np.hanning(N);W=win[:,None]*win[None,:];xx,yy=np.meshgrid(np.fft.fftfreq(N,D),np.fft.fftfreq(N,D));freq=np.hypot(xx,yy);edges=specsource['band_edges_per_m'];masks=[(freq>=a)&(freq<b)&(freq>0) for a,b in zip(edges[:-1],edges[1:])];assert sum(int(x.sum()) for x in masks)==M-1;arrays={};report={};gate_tables={}
source_fn(W4/'probe.py',{'minimax','d8_eval','pl_eval','spectral','eval_field'},globals())
H0=np.fromfile(OUT/'initial.bin',dtype='<f8').reshape(N,N);Hc=np.fromfile(OUT/'coarse-final.bin',dtype='<f8').reshape(N,N);Hf=np.fromfile(OUT/'fine-final.bin',dtype='<f8').reshape(N,N);assert np.isfinite(H0).all() and np.all(H0>=0) and np.max(H0)<=.5
_=eval_field(H0,'initial');_=eval_field(Hc,'coarse');_=eval_field(Hf,'fine')
# Independently actual strict raw route hierarchy at fixed .25km², both conventions.
def raw_stream(h,receiver,w,th=250000.):
 h=h.ravel();r=receiver;order=np.argsort(h,kind='stable');a=w.copy();pos=np.empty(M,np.int64);pos[order]=np.arange(M);ii=np.flatnonzero(r>=0);assert np.all(pos[r[ii]]<pos[ii]) and np.all(h[ii]>h[r[ii]])
 for i in order[::-1]:
  j=r[i]
  if j>=0:a[j]+=a[i]
 assert abs(a[r<0].sum()-w.sum())/w.sum()<1e-11;active=a>=th;ii=np.flatnonzero(active&(r>=0));g=np.bincount(r[ii],minlength=M);mxx=np.zeros(M,int);ct=np.zeros(M,int);st=np.zeros(M,int)
 for i in order[::-1]:
  if not active[i]:continue
  z=1 if mxx[i]==0 else mxx[i]+(ct[i]>=2);st[i]=z;j=r[i]
  if j>=0:
   assert active[j]
   if z>mxx[j]:mxx[j]=z;ct[j]=1
   elif z==mxx[j]:ct[j]+=1
 length=float(np.hypot(ii//N-r[ii]//N,ii%N-r[ii]%N).sum()*D)
 return dict(confluences=int(np.count_nonzero(g>=2)),max_strahler=int(st.max()),qualified_length_m=length,max_area_m2=float(a.max()))
w=np.ones(N);w[[0,-1]]=.5;d8w=(w[:,None]*w[None,:]).ravel()*D**2;raw_stats={}
for stage in ('initial','coarse','fine'):
 raw_stats[stage]={}
 for k in ('f64','f32'):
  z=arrays[(stage,k)];raw_stats[stage][k]={'D8':raw_stream(z['H'],z['D8']['raw'],d8w),'PL_world':raw_stream(z['H'],z['world']['raw'],worldweights[k])}
# Hard final safety independently from all old source-shape statistics.
physical={};good=bool(run['time_sensitivity_pass']);branchgood=True
for stage in ('coarse','fine'):
 physical[stage]={}
 for k in ('f64','f32'):
  z=arrays[(stage,k)]['H'];assert np.all(z[boundary]==0);items=[r for r in gate_tables[stage][k] if r['kind'] in ('geometry','storage')];shape=report[stage][k]['surface']['slope_deg_p10_p50_p90_p99_max'];hp=bool(np.isfinite(z).all() and np.min(z)>=0 and np.max(z)<=100.5+1e-9 and all(math.isfinite(s) and 0<=s<90 for s in shape));passhard=hp and all(r['pass_gate'] for r in items);good=good and passhard
  cur=raw_stats[stage][k];initial=raw_stats['initial'][k];bp=all(v['confluences']>=1 and v['max_strahler']>=2 and v['qualified_length_m']>0 and (v['confluences']>initial[key]['confluences'] or v['max_strahler']>initial[key]['max_strahler']) for key,v in cur.items());branchgood=branchgood and bp;physical[stage][k]=dict(max_H_m=float(np.max(z)),min_H_m=float(np.min(z)),physical_height_slopes_pass=hp,storage_geometry_gates=items,hard_pass=bool(passhard),raw_branch_improvement_pass=bool(bp))
# Same predeclared W6 joint score blocks, diagnostic only; no relief source lower override to pass.
keys_macro=['relief_m','r5_m','r16_m'];keys_slope=['slope_med_deg','slope_p90_deg','lap_p10_per_m','lap_p90_per_m'];keys_spectral=['spectral_band_'+str(i) for i in (2,3,4,5,6)];keys_hydro=['D8_density025','D8_density1','PL_source_density025','PL_source_density1','D8_branches025','PL_source_branches025'];blocks={'macro':keys_macro,'slope_curvature':keys_slope,'texture':keys_spectral,'hydro':keys_hydro};kd=sum(blocks.values(),[])
refrows=[];plmap={(v['region'],v['row'],v['col']):v for v in source['pl']['windows']};spmap={(v['region'],v['row'],v['col']):v for v in specsource['window_statistics']}
for reg,g in source['local']['source'].items():
 for key,row in g['aggregate_windows'].items():
  i,j=map(int,key.split(','));q=plmap[(reg,i,j)];sp=spmap[(reg,i,j)];vals={k:row[k] for k in keys_macro+keys_slope};vals.update({nam:sp['bands_m2'][z] for nam,z in zip(keys_spectral,(2,3,4,5,6))});vals.update(D8_density025=row['density025'],D8_density1=row['density1'],PL_source_density025=q['conditioned']['streams']['250000']['density_km_km2'],PL_source_density1=q['conditioned']['streams']['1000000']['density_km_km2'],D8_branches025=row['branches025'],PL_source_branches025=q['conditioned']['streams']['250000']['branches']);refrows.append((reg,i,j,vals))
def trans(k,v):
 if k in keys_macro:return math.log(max(v,1e-8))
 if k.startswith('slope'):return float(v)
 if k.startswith('lap'):return math.asinh(v/.001)
 if k in keys_spectral:return math.log(max(v,1e-8))
 if 'density' in k:return math.log1p(v/.1)
 return math.log1p(v)
train=np.array([[trans(k,v[k]) for k in kd] for reg,i,j,v in refrows if reg=='central']);q25,med,q75=np.quantile(train,[.25,.5,.75],axis=0);scale=np.maximum((q75-q25)/1.349,.1)
def score(v):
 z=np.abs((np.array([trans(k,v[k]) for k in kd])-med)/scale);out={};i=0
 for key,ls in blocks.items():out[key]=float(z[i:i+len(ls)].mean());i+=len(ls)
 return dict(block_scores=out,overall=max(out.values()))
hold=[dict(region=reg,row=i,col=j,**score(v)) for reg,i,j,v in refrows if reg!='central'];threshold=max(x['overall'] for x in hold);joint={stage:{k:score({r['name']:r['value'] for r in rr if r['name'] in kd}) for k,rr in gate_tables[stage].items()} for stage in ('coarse','fine')}
preview=bool(good and branchgood);result=dict(status='LOW_RELIEF_PRINCIPLE_PREVIEW_ELIGIBLE_NOT_SOURCE_SCALE' if preview else 'HOLD_NUMERICAL_OR_RAW_BRANCH_GATE_NO_PREVIEW',source_scale_art_HOLD=True,old_W6_preview_not_relaxed=True,plan_sha256=sha(OUT/'PLAN.md'),spec_sha256=sha(OUT/'spec.json'),probe_sha256=sha(OUT/'probe.cpp'),binary_sha256=sha(OUT/'probe'),synthetic_units_sha256=sha(OUT/'synthetic-units.json'),source_gate_code_sha256=sha(W4/'probe.py'),diagnostics_sha256=sha(__file__),source_hashes={k:h for k,(f,h) in refs.items()},source_pitch_m=8000/255.,actual_pitch_m=D,source_spectral_mode_counts=specsource['valid_modes'],actual_spectral_mode_counts=[int(f.sum()) for f in masks],run_summary=run,step_summary=steps,geometry=geom,physical_hard=physical,time_sensitivity_pass=run['time_sensitivity_pass'],both_hard_pass=bool(good),raw_streams=raw_stats,raw_branch_improvement_pass=bool(branchgood),conditional_preview_eligible=preview,metrics=report,old51_gate_tables_diagnostic=gate_tables,joint_descriptive=dict(threshold=threshold,candidate=joint,previously_seen_holdout_source_only=True,not_acceptance_gate=True),rendered=False,main_changed=False,wall_s=time.monotonic()-T,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
(OUT/'evidence.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({k:result[k] for k in ('status','time_sensitivity_pass','both_hard_pass','raw_streams','raw_branch_improvement_pass','conditional_preview_eligible','wall_s','peak_rss_mib')},indent=2))
