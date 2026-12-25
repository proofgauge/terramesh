import sys,json,hashlib,time
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parent.parent
src=base/'terramesh-judea-dem-reference-private-20261225'
sys.path.insert(0,str(src))
import metrics as m
here=Path(__file__).resolve().parent
start=time.monotonic()
source={}
def diag(h):
 h=np.asarray(h,dtype=np.float64)
 assert h.shape==(65,65) and np.isfinite(h).all() and not np.any(h==-32768)
 surf,_=m.surface(h);f=m.route(h);raw=m.flow_metrics(f,h,np.argsort(h.ravel(),kind='stable'));fill,dest,order=m.flood(h);cond=m.flow_metrics(dest,fill,order)
 dif=fill-h
 return dict(relief_m=surf['relief_m'],slope_med_deg=surf['slope_deg_p10_p50_p90_p99_max'][1],slope_p90_deg=surf['slope_deg_p10_p50_p90_p99_max'][2],lap_p10_per_m=surf['laplacian_per_m_p10_p50_p90'][0],lap_p90_per_m=surf['laplacian_per_m_p10_p50_p90'][2],r5_m=surf['local_relief_m_p10_p50_p90']['5'][1],r16_m=surf['local_relief_m_p10_p50_p90']['16'][1],raw_outlet=raw['raw_or_conditioned_outlet_area_fraction'],raw_stops=raw['interior_stops'],fill_fraction=float(np.mean(dif>0)),mean_fill_m=float(dif.mean()),max_fill_m=float(dif.max()),density025=cond['stream_thresholds']['250000']['drainage_density_km_per_km2'],density1=cond['stream_thresholds']['1000000']['drainage_density_km_per_km2'],branches025=cond['stream_thresholds']['250000']['confluence_cells'])
for region in ('central','south-holdout','north-holdout'):
 p=src/(region+'-256.npy');h=np.load(p,allow_pickle=False);assert h.shape==(256,256)
 arr={}
 for x in (0,95,191):
  for y in (0,95,191):
   arr[f'{x},{y}']=diag(h[x:x+65,y:y+65])
 source[region]={'input_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'aggregate_windows':arr}
p=base/'terramesh-w2-constrained-thalweg-private-20261225'/'height-f32.npy';w=diag(np.load(p,allow_pickle=False))
allwin=[v for reg in source.values() for v in reg['aggregate_windows'].values()]
summary={k:dict(source_min_p10_median_p90_max=np.quantile([a[k] for a in allwin],[0,.1,.5,.9,1]).tolist(),w2=v) for k,v in w.items()}
res={'source_diagnostic':'27 fixed open-boundary 2.008km windows, no raw geometry in output','dx_m':m.D,'metric_source_sha256':hashlib.sha256((src/'metrics.py').read_bytes()).hexdigest(),'source':source,'w2_height_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'w2':w,'summary':summary,'elapsed_s':time.monotonic()-start}
(here/'evidence.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
print(json.dumps(summary,indent=2));print('elapsed',res['elapsed_s'])
