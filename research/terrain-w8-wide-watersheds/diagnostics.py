"""Read back one W8 paired domain. Fixed crops, inherited vs local vs same-parent contribution."""
from pathlib import Path
import sys,ast,hashlib,json,math,time,resource,heapq,importlib.util
import numpy as np
from crop_graph import mask_crop,area_weights,parent_inside_weights,accumulate,inherited_graph,active_mass
T=time.monotonic();OUT=Path(__file__).resolve().parent;BASE=OUT.parent;W4=BASE/'terramesh-w4-nonperiodic-ribbons-private-20261225';W5=BASE/'terramesh-w5-positive-poisson-private-20261225';W7=BASE/'terramesh-w7-spl-diffusion-private-20261225';sys.path.insert(0,str(W5));from poisson_operator import grid,geometry,areas
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
checks={OUT/'PLAN.md':'bbbe953535ef5df4e42d7e55edaa4d733459005bfcbfb49dc5a53360060d234d',OUT/'spec.json':'5449e1e9dff047ebf5a0a6b39b22def82c277dab34f65b4102ca960f933f60c1',OUT/'probe.cpp':'3de15f5fab06684eaf00ccf87c5636cf8f12608f92420bc5b4bfbdabb7e6957a',OUT/'probe':'c0f75a36caed501004ee79e26eee59482ed73e8a88862decbd60af2256051bf1',OUT/'synthetic-units.jsonl':'70c13d41ca826741710fe5ab48d7573346ab54c4ed24fe9113c139e33e991105',OUT/'crop-selftest.json':'a2ea2aef2bb0739ce8d7fe8616e80d4377a1f11efc0112a9e8e2328ee3763cb5',OUT/'crop_graph.py':'599ea0491ceaf1ab0f49c841dac11ef39c9accba555b3293828e9a752a032f3b',W7/'initial.bin':'676e3ee7d5bd692a222465cd36f058677e4ddb63d65d89406c135e9dba9f39d1',W7/'probe.cpp':'5d726832ace4bf00e1c3aee1b0017c81eda1eaf594ef00f3cb4641cf896c0fe4',W7/'diagnostics.py':'b450b4bd673ea50c0f7d3d455ee7b5e0cb1b5414f383236459370d45cb81373f',W4/'probe.py':'1ffad7fe33d0f5207d0319b7eb2c030d1f7dcb0dd60ca6f6be97ffc858aa2d3c',W5/'poisson_operator.py':'689646225efb774319af577f1349072c412b03eea01e84c1c8a992fab7e724cb'}
for p,h in checks.items():assert sha(p)==h
assert json.loads((OUT/'crop-selftest.json').read_text())['status']=='PASS_SYNTHETIC_CROP_GRAPH_ONLY';P=json.loads((OUT/'spec.json').read_text());S=json.loads((W4/'spec.json').read_text());NG=P['N'];D=P['dx'];MG=NG*NG;N=P['crop_size'];M=N*N;L=(N-1)*D;assert NG==257 and N==65 and D==31.25
run=json.loads((OUT/'run-summary.json').read_text());assert run['status']=='PAIRED_RUN_COMPLETE';steps={}
for k,n in [('coarse',250),('fine',500)]:
 rr=[json.loads(line) for line in (OUT/f'{k}-steps.jsonl').read_text().splitlines()];assert len(rr)==n and rr[-1]['time_yr']==20000 and all(r['step']==i+1 for i,r in enumerate(rr));assert all(r['step_ledger_relative']<=1e-10 and r['cum_ledger_relative']<=1e-10 and r['implicit_residual_m']<=1e-10 and r['virtual_area_relative']<=1e-10 for r in rr);steps[k]=dict(steps=n,sha256=sha(OUT/f'{k}-steps.jsonl'),max_virtual_fill_m=max(r['virtual_fill_max_m'] for r in rr),final_virtual_nonF_edge_fraction=rr[-1]['virtual_non_actual_F_edge_fraction'],max_virtual_nonF_edge_fraction=max(r['virtual_non_actual_F_edge_fraction'] for r in rr),max_ponded=max(r['ponded_identity_nodes'] for r in rr),max_SPL_step_m=max(r['max_SPL_step_m'] for r in rr))
# Exact initial digest, independent deterministic coordinate readback. No new terrain output.
init=np.fromfile(OUT/'initial.bin',dtype='<f8').reshape(NG,NG);old=np.fromfile(W7/'initial.bin',dtype='<f8').reshape(65,65);assert init[97:160,97:160].tobytes()==old[1:-1,1:-1].tobytes()
mask=(1<<64)-1
def outside(r,c):
 z=((20261225^0xD1B54A32D192ED03^((r<<32)|c))+0x9E3779B97F4A7C15)&mask;z=((z^(z>>30))*0xBF58476D1CE4E5B9)&mask;z=((z^(z>>27))*0x94D049BB133111EB)&mask;z^=z>>31;return .5*((z>>11)/2**53)
outer=(init[0].tobytes()+init[-1].tobytes()+init[:,0].tobytes()+init[:,-1].tobytes());assert not any(outer);ncheck=0;ring=[]
for r in range(1,NG-1):
 for c in range(1,NG-1):
  if 97<=r<=159 and 97<=c<=159:continue
  assert init[r,c]==outside(r,c);ncheck+=1
  if 96<=r<=160 and 96<=c<=160 and (r in (96,160) or c in (96,160)):ring.append(float(init[r,c]))
init_e=dict(center_exact_bits=63**2,outside_hash_checked=ncheck,old_ring_generated_nodes=len(ring),old_ring_nonzero=sum(x!=0 for x in ring),old_ring_mean=float(np.mean(ring)),outer_exact_zero=True,initial_sha256=sha(OUT/'initial.bin'))
# Global exact V/F and actual parent graphs (the C++ graph generation is already completed).
xyG,FG,boundG=grid(NG,D);H={'coarse':np.fromfile(OUT/'coarse-final.bin',dtype='<f8').reshape(NG,NG),'fine':np.fromfile(OUT/'fine-final.bin',dtype='<f8').reshape(NG,NG)};np.save(OUT/'global-faces.npy',FG,allow_pickle=False)
md=[x for x in json.loads((OUT/'global-graphs.json').read_text()) if x is not None];meta={x['name']:x for x in md};assert len(meta)==16
global_hard={};hard=True;center_parent={};inherited={c:{} for c in P['crops']};central_branch={};sourcehard={'D8':[.014485207100591724,.01024199897720969,3.1679595947265633],'PL':[.02044970414201185,.015303701162338257,3.4386352539062504]}
for stage,H0 in H.items():
 global_hard[stage]={}
 for k,dt in [('f64',np.float64),('f32',np.float32)]:
  h=H0.astype(dt).ravel().astype(float);V=np.c_[xyG,h].astype(dt);np.save(OUT/f'global-{stage}-V-{k}.npy',V,allow_pickle=False);g=geometry(V[:,:2],FG,NG);v=V[FG].astype(float);nn=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0]);g['finite_world_faces_positive']=bool(np.all(np.isfinite(nn)) and np.all(nn[:,2]>0));g['physical_height_pass']=bool(np.min(h)>=0 and np.max(h)<=100.5+1e-9 and np.all(h[boundG]==0));gp=all(g[x] for x in ('pass_geometry','finite_world_faces_positive','physical_height_pass'));hard=hard and gp;global_hard[stage][k]=dict(geometry=g,graphs={})
  for label,pl in [('D8',False),('PL',True)]:
   unit=15625/(96 if pl else 64);weights=area_weights(NG,pl);assert abs(weights.sum()*unit-64000000.)<1e-7
   for mode in ('raw','virtual'):
    name=f'{stage}-{k}-{label}-{mode}';md0=meta[name];recv=np.fromfile(OUT/f'{name}-receiver.i32',dtype='<i4');ac=np.fromfile(OUT/f'{name}-accum_units.i32',dtype='<i4');order=np.fromfile(OUT/f'{name}-order.i32',dtype='<i4');s25=np.fromfile(OUT/f'{name}-strahler025.i32',dtype='<i4');s1=np.fromfile(OUT/f'{name}-strahler1.i32',dtype='<i4');assert all(q.shape==(MG,) for q in (recv,ac,order,s25,s1));ii=np.flatnonzero(recv>=0);jj=recv[ii];pos=np.empty(MG,np.int32);pos[order]=np.arange(MG);assert np.unique(order).size==MG and np.all(pos[jj]<pos[ii]) and np.all(recv[boundG]<0);dr=jj//NG-ii//NG;dc=jj%NG-ii%NG;assert np.all(np.maximum(abs(dr),abs(dc))==1);assert not pl or np.all(dr*dc>=0);assert np.array_equal(accumulate(recv,order,weights),ac)
    if mode=='raw':assert np.all(h[ii]>h[jj]);store=None
    else:
     f=np.fromfile(OUT/f'{name}-fill.bin',dtype='<f8');assert f.shape==(MG,) and np.all(f>=h) and np.all(f[ii]>=f[jj]) and np.all(boundG[recv<0]);dif=f-h;store=[float(np.mean(dif>0)),float(np.dot(weights,dif)/weights.sum()) if pl else float(dif.mean()),float(dif.max())];assert np.allclose(store,[md0['storage_changed_fraction'],md0['storage_mean_m'],md0['storage_max_m']],rtol=0,atol=1e-11);sp=all(x<=c for x,c in zip(store,sourcehard[label]));hard=hard and sp
    global_hard[stage][k]['graphs'][label+'_'+mode]=dict(rank_area_actual_pass=True,storage=store,storage_hard_pass=(sp if store is not None else None),metadata=md0)
    for crop,(rr,cc) in P['crops'].items():
     zz={str(th):inherited_graph(NG,rr,cc,N,pl,th,recv,ac,st) for th,st in [(250000,s25),(1000000,s1)]};inherited[crop][name]=zz
     if crop=='central' and mode=='raw':central_branch[name]=dict(global_branch=int(md0['streams']['250000']['branches']),global_strahler=int(md0['streams']['250000']['strahler']),strict_internal_confluence=zz['250000']['strict_internal_confluence_count'],qualified_in_view_count=zz['250000']['qualified_in_view_count'],qualified_in_view=zz['250000']['qualified_in_view'],pass_gate=bool(md0['streams']['250000']['branches']>=1 and md0['streams']['250000']['strahler']>=2 and zz['250000']['qualified_in_view_count']>=1))
    inside=accumulate(recv,order,parent_inside_weights(NG,96,96,65,pl));assert np.all(inside<=ac);crop=lambda a:a.reshape(NG,NG)[96:161,96:161].copy();central_parent[name]=dict(global_count=crop(ac),inside_count=crop(inside),external_count=crop(ac-inside),unit=unit)
    for nam,arr in [('global',ac),('inside_on_parent',inside),('external',ac-inside)]:np.save(OUT/f'central-{name}-{nam}-accum_units.npy',crop(arr),allow_pickle=False)
  assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024<=256.,'memory budget'
# Fixed same time global hard; crop time sensitivity diagnostic all5.
hard=hard and bool(run['time_sensitivity_pass']);cenpass=bool(len(central_branch)==8 and all(x['pass_gate'] for x in central_branch.values()));global_time=run['same_time_rms_difference_m'];crop_time={}
for name,(r,c) in P['crops'].items():
 z=H['coarse'][r:r+65,c:c+65]-H['fine'][r:r+65,c:c+65];crop_time[name]=dict(rms_m=float(np.sqrt(np.mean(z*z))),max_abs_m=float(np.max(np.abs(z))),meets_W7_same_time_diagnostic=bool(np.sqrt(np.mean(z*z))<=2 and np.max(abs(z))<=10))
# Exact same 65 crop diagnostics as W7 with actual pitch and no source geometry resampling.
loc=source['local']['summary'];ps=source['pl']['summary'];dirs=source['dir']['source_27_windows'];specsource=source['spectrum'];caps=S['storage_D8_upper'];pcaps=S['storage_PL_upper']
def modload(path,name):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m
m=modload(BASE/refs['metrics_code'][0],'metrics_fixed');m.D=D
# AST-only user-owned existing W7 local functions for same metrics and exact PL convention.
def source_fn(path,names,env):
 tree=ast.parse(path.read_text(),filename=str(path));sub=ast.Module(body=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in names],type_ignores=[]);exec(compile(sub,str(path),'exec'),env);return env
cs=source_fn(BASE/refs['cross_code'][0],{'height','stat'},{'np':np,'m':m});bs=source_fn(BASE/refs['branches_code'][0],{'graph'},{'np':np,'math':math,'m':m,'D':D})
# Preserve correct local globals used by W7 comparator.
xy64,F,boundary=grid(N,D);geom={};worldweights={};worldadj={};OFF=((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(1,1));weights=np.bincount(F.ravel(),minlength=M).astype(np.int64);adj=[[] for _ in range(M)]
for i in range(M):
 r,c=divmod(i,N)
 for dr,dc in OFF:
  y,x=r+dr,c+dc
  if 0<=y<N and 0<=x<N:adj[i].append((y*N+x,D*math.hypot(dr,dc),dr,dc))
for k,dt in [('f64',np.float64),('f32',np.float32)]:
 xy=xy64.astype(dt).astype(float);gg=geometry(xy,F,N);assert gg['pass_geometry'];geom[k]=gg;A,w=areas(xy,F);worldweights[k]=w;worldadj[k]=[[(j,float(np.linalg.norm(xy[i]-xy[j])),dy,dx) for j,l,dy,dx in adj[i]] for i in range(M)]
source_fn(W7/'diagnostics.py',{'route','flow'},globals());pns=dict(adj=adj,weights=weights,route=route,flow=flow);win=np.hanning(N);W=win[:,None]*win[None,:];xx,yy=np.meshgrid(np.fft.fftfreq(N,D),np.fft.fftfreq(N,D));freq=np.hypot(xx,yy);edges=specsource['band_edges_per_m'];masks=[(freq>=a)&(freq<b)&(freq>0) for a,b in zip(edges[:-1],edges[1:])];arrays={};report={};gate_tables={}
source_fn(W4/'probe.py',{'minimax','d8_eval','pl_eval','spectral','eval_field'},globals());center_local={}
for crop,(r,c) in P['crops'].items():
 for stage,H0 in H.items():
  name=stage+'-'+crop;_=eval_field(H0[r:r+65,c:c+65],name)
  if crop=='central':
   for k in ('f64','f32'):
    C=arrays[(name,k)];h=C['H'];
    for label,pl,typ in [('D8',False,'D8'),('PL',True,'PL')]:
     w=area_weights(65,pl);unit=15625/(96 if pl else 64)
     for mode,key in [('raw','raw'),('virtual','cond')]:
      rr=C[typ][key];v=C[typ]['fill'] if mode=='virtual' else h
      # equal fill plateau: use topological order based on explicit receiver chain via donors.
      indeg=np.bincount(rr[rr>=0],minlength=M).copy();todo=list(np.flatnonzero(indeg==0));donorfirst=[]
      while todo:
       j=todo.pop();donorfirst.append(j);q=rr[j]
       if q>=0:
        indeg[q]-=1
        if indeg[q]==0:todo.append(int(q))
      assert len(donorfirst)==M;order=np.array(donorfirst[::-1],np.int32);local_count=accumulate(rr,order,w).reshape(65,65);gname=f'{stage}-{k}-{label}-{mode}';ref=central_parent[gname];ip=ref['inside_count'];gg=ref['global_count'];ext=ref['external_count'];diff=ip-local_count;np.save(OUT/f'central-{gname}-crop-local-reroute-accum_units.npy',local_count,allow_pickle=False);np.save(OUT/f'central-{gname}-inside_minus_reroute-accum_units.npy',diff,allow_pickle=False);rec=dict(unit_m2=unit,global_max_area_m2=float(gg.max()*unit),inside_on_parent_max_area_m2=float(ip.max()*unit),external_max_area_m2=float(ext.max()*unit),external_nonzero_nodes=int(np.count_nonzero(ext)),local_reroute_max_area_m2=float(local_count.max()*unit),inside_minus_reroute_p10_p50_p90_m2=np.quantile(diff*unit,[.1,.5,.9]).tolist(),inside_minus_reroute_max_abs_m2=float(np.max(np.abs(diff))*unit),threshold025_global_active=int(np.count_nonzero(active_mass(gg,pl,250000))),threshold025_inside_active=int(np.count_nonzero(active_mass(ip,pl,250000))),threshold025_local_reroute_active=int(np.count_nonzero(active_mass(local_count,pl,250000))));center_local[gname]=rec
  assert resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024<=256.,'memory budget'
# Actual central global raw in-view condition is sole structural preview screen, old source-scale remains HOLD.
preview=bool(hard and cenpass);status='CENTRAL_LOW_RELIEF_DIAGNOSTIC_PREVIEW_ELIGIBLE_NOT_SOURCE_SCALE' if preview else 'HOLD_GLOBAL_HARD_OR_CENTRAL_TRUE_IN_VIEW_BRANCH_NO_PREVIEW'
out=dict(status=status,source_scale_art_HOLD=True,plan_sha256=sha(OUT/'PLAN.md'),spec_sha256=sha(OUT/'spec.json'),probe_sha256=sha(OUT/'probe.cpp'),diagnostics_sha256=sha(__file__),source_hashes={k:h for k,(f,h) in refs.items()},initial_readback=init_e,run_summary=run,step_summary=steps,global_hard=global_hard,global_hard_pass=bool(hard),central_in_view_raw_branch=central_branch,central_branch_pass=cenpass,conditional_preview_eligible=preview,crop_time_sensitivity_diagnostic=crop_time,crop_inherited=inherited,central_same_parent_area_diagnostic=center_local,crop_local_metrics=report,crop_old51_tables=gate_tables,source_pitch_m=8000/255.,actual_pitch_m=D,source_spectral_counts=specsource['valid_modes'],actual_spectral_counts=[int(x.sum()) for x in masks],rendered=False,main_changed=False,wall_s=time.monotonic()-T,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
(OUT/'evidence.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(dict(status=status,global_hard_pass=hard,central_branch_pass=cenpass,central_raw_counts={k:{x:v[x] for x in ('global_branch','global_strahler','strict_internal_confluence','qualified_in_view_count','pass_gate')} for k,v in central_branch.items()},crop_time=crop_time,conditional_preview_eligible=preview,wall_s=out['wall_s'],peak_rss_mib=out['peak_rss_mib']),indent=2))
