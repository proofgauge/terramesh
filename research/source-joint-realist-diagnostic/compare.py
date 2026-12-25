from pathlib import Path
import json,numpy as np,hashlib
p=Path(__file__).resolve().parent;base=p.parent
paths=[base/'terramesh-local-scale-diagnostic-private-20261225/evidence.json',base/'terramesh-source-pl-local-scale-private-20261225/evidence.json',base/'terramesh-w4-nonperiodic-ribbons-private-20261225/source-spectral-65.json']
d,pl,sp=[json.loads(x.read_text()) for x in paths];windows={}
for r,v in d['source'].items():
 for ij,w in v['aggregate_windows'].items():windows[(r,*map(int,ij.split(',')))]={'d':w}
for x in pl['windows']:windows[(x['region'],x['row'],x['col'])]['pl']=x
for x in sp['window_statistics']:windows[(x['region'],x['row'],x['col'])]['sp']=x
assert len(windows)==27 and all(set(x)=={'d','pl','sp'} for x in windows.values())
def vector(v):
 d=v['d'];p=v['pl'];s=v['sp']
 return np.asarray([d[k] for k in ('relief_m','slope_med_deg','slope_p90_deg','lap_p10_per_m','lap_p90_per_m','r5_m','r16_m')]+[s['rms']]+[np.log1p(s['bands_m2'][i]) for i in range(2,7)]+[d['density025'],d['density1'],p['conditioned']['streams']['250000']['density_km_km2'],p['conditioned']['streams']['1000000']['density_km_km2'],d['branches025'],p['conditioned']['streams']['250000']['branches']]+[p['conditioned']['streams']['250000']['length_fractions'][k] for k in ('NS','EW','same_sign_diag')])
names=['relief','slope_med','slope_p90','lap_p10','lap_p90','r5','r16','RMS','logPSD2','logPSD3','logPSD4','logPSD5','logPSD6','D8den025','D8den1','PLden025','PLden1','D8branch','PLbranch','PL_NS','PL_EW','PL_diag_same']
groups={'morphology':slice(0,7),'spectrum':slice(7,13),'drainage':slice(13,22)}
rows=[];models={}
for region in ('central','south-holdout','north-holdout'):
 train=np.stack([vector(v) for k,v in windows.items() if k[0]!=region]); med=np.median(train,axis=0);q10,q90=np.quantile(train,[.1,.9],axis=0);scale=np.maximum((q90-q10)/2,1e-9*np.maximum(1,np.abs(med)));models[region]={'training_source_regions':[r for r in ('central','south-holdout','north-holdout') if r!=region],'median':med.tolist(),'scale':scale.tolist()}
 for k,v in sorted(windows.items()):
  if k[0]!=region:continue
  z=np.abs((vector(v)-med)/scale);g={name:float(np.sqrt(np.mean(z[s]**2))) for name,s in groups.items()};score=max(*g.values(),float(z.max()/3))
  rows.append(dict(region=region,row=k[1],col=k[2],score=score,groups=g,max_feature_name=names[int(np.argmax(z))],max_feature_z=float(z.max())))
score=np.asarray([r['score'] for r in rows]);th=float(np.quantile(score,.9));summary=dict(score_min_p10_p50_p90_max=np.quantile(score,[0,.1,.5,.9,1]).tolist(),descriptive_threshold_p90=th,within_threshold=int(np.count_nonzero(score<=th)),N=len(rows),regions={r:np.quantile([a['score'] for a in rows if a['region']==r],[0,.5,.9,1]).tolist() for r in models})
out={'scope':'source-only cross-region descriptive calibration, not a production pass or old gate change','source_hashes':[hashlib.sha256(x.read_bytes()).hexdigest() for x in paths],'feature_names':names,'models':models,'summary':summary,'windows':rows}
(p/'evidence.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(summary,indent=2))
