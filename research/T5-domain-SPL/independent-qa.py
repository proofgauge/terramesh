from pathlib import Path
import sys,json,hashlib,time,numpy as np,importlib.util
from scipy.stats import wasserstein_distance
p=Path(__file__).resolve().parent
sr=p.parent/'terramesh-judea-dem-reference-private-20261225'
spec=importlib.util.spec_from_file_location('reference_metrics',sr/'metrics.py');b=importlib.util.module_from_spec(spec);spec.loader.exec_module(b)
path=Path(sys.argv[1]);h=np.load(path,allow_pickle=False).astype(float);assert h.shape==(640,640) and np.isfinite(h).all()
d=json.load(open(sr/'metrics.json'))['results'];r={};start=time.monotonic()
refs={k:np.load(sr/(k+'-256.npy'),allow_pickle=False).astype(float) for k in ('central','south-holdout','north-holdout')}
for name,z in [('inner',h[192:448,192:448]),('central384',h[128:512,128:512])]:
 s,sl=b.surface(z);f=b.route(z);raw=b.flow_metrics(f,z,np.argsort(z.ravel(),kind='stable'));filled,dd,order=b.flood(z);condition=b.flow_metrics(dd,filled,order);delta=filled-z
 fill=dict(changed=float(np.mean(delta>0)),mean=float(delta.mean()),max=float(delta.max()))
 density=[condition['stream_thresholds'][str(t)]['drainage_density_km_per_km2'] for t in (250000,1000000,4000000)]
 val=dict(relief=s['relief_m'],med=s['slope_deg_p10_p50_p90_p99_max'][1],p90=s['slope_deg_p10_p50_p90_p99_max'][2],p99=s['slope_deg_p10_p50_p90_p99_max'][3],HI=s['hyps_integral'],rel5=s['local_relief_m_p10_p50_p90']['5'][1],rel16=s['local_relief_m_p10_p50_p90']['16'][1],rel32=s['local_relief_m_p10_p50_p90']['32'][1],density25=density[0],density1=density[1],density4=density[2],lap10=s['laplacian_per_m_p10_p50_p90'][0],lap90=s['laplacian_per_m_p10_p50_p90'][2],fill_changed=fill['changed'],fill_mean=fill['mean'],fill_max=fill['max'])
 bounds={'inner':{'relief':(438.30,602.56),'med':(8.0337,12.3073),'p90':(16.7918,22.2506),'p99':(0,33.7648),'HI':(.4406,.6653),'rel5':(47.761,70.291),'rel16':(108.637,151.020),'rel32':(175.527,223.242),'density25':(1.1877,1.4830),'density1':(.5555,.8093),'density4':(.2301,.3927),'lap10':(-.007803,-.002244),'lap90':(.00204,.007211),'fill_changed':(0,.017003),'fill_mean':(0,.032343),'fill_max':(0,15.4953)},
 'central384':{'relief':(598.576,909.580),'med':(7.976,11.891),'p90':(17.487,22.608),'density25':(1.199,1.549),'density1':(.6228,.8235),'fill_changed':(0,.014875),'fill_mean':(0,.02728),'fill_max':(0,25.512)}}[name]
 gates={k:lo<=val[k]<=hi for k,(lo,hi) in bounds.items()}
 if name=='inner':
  for q,ref in refs.items():
   srsl=b.surface(ref)[1];W=float(wasserstein_distance(sl.ravel(),srsl.ravel()));v0=d['synthetic-H0']['slope_wasserstein_deg_vs_refs'][q+'-256'];v1=d['synthetic-T3']['slope_wasserstein_deg_vs_refs'][q+'-256']
   val['W1_'+q]=W;gates['W1_'+q]=W<min(v0,v1)
 r[name]=dict(values=val,bounds=bounds,gates=gates,surface=s,raw_d8=raw,conditioned_d8=condition,fill=fill)
 print(name,'gates',sum(gates.values()),'/',len(gates),'failed',{k:round(val[k],6) for k,z in gates.items() if not z},flush=True)
out=dict(candidate_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),wall_s=time.monotonic()-start,scope='new T5 independent measured-source screen, no old-gate changes, no render/quality inference',results=r,passed=all(all(z['gates'].values()) for z in r.values()))
(p/'evidence.json').write_text(json.dumps(out,indent=2,default=lambda z:z.item() if isinstance(z,np.generic) else str(z)));print('PASS',out['passed'])
