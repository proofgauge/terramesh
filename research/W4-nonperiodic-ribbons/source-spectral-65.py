"""Fixed 27 pre-existing source windows; summary only, independent of candidate."""
from pathlib import Path
import numpy as np,json,hashlib
p=Path(__file__).resolve().parent;src=p.parent/'terramesh-judea-dem-reference-private-20261225';d=8000/255.;edges=np.array([0,1/8000,1/4000,1/2000,1/1000,1/500,1/250,1/125,1/62.745098,1.0]);out=[]
n=65;Y,X=np.meshgrid((np.arange(n)-(n-1)/2)*d,(np.arange(n)-(n-1)/2)*d,indexing='ij');A=np.stack((np.ones(n*n),X.ravel(),Y.ravel()),1);w0=np.hanning(n);w=w0[:,None]*w0[None,:];xx,yy=np.meshgrid(np.fft.fftfreq(n,d),np.fft.fftfreq(n,d));freq=np.hypot(xx,yy); masks=[(freq>=a)&(freq<b)&(freq>0) for a,b in zip(edges[:-1],edges[1:])];counts=[int(m.sum()) for m in masks];assert sum(counts)==n*n-1
for name in ('central','south-holdout','north-holdout'):
 f=src/(name+'-256.npy');hs=hashlib.sha256(f.read_bytes()).hexdigest();h0=np.load(f,allow_pickle=False).astype(float)
 for u in (0,95,191):
  for v in (0,95,191):
   h=h0[u:u+65,v:v+65];coef=np.linalg.lstsq(A,h.ravel(),rcond=None)[0];res=h-(A@coef).reshape(n,n);f=np.fft.fft2(res*w);power=abs(f)**2/(n*n*np.sum(w*w));out.append(dict(region=name,row=u,col=v,source_sha256=hs,rms=float(res.std()),bands_m2=[float(power[m].sum()) for m in masks]))
summary=dict(source_only=True,method_source_sha256=hashlib.sha256((p.parent/'terramesh-3km-source-diagnostic-private-20261225'/'spectral_local.py').read_bytes()).hexdigest(),rms_p0_p10_p50_p90_p100=np.quantile([r['rms'] for r in out],[0,.1,.5,.9,1]).tolist(),bandpower_p10_p50_p90_m2=np.quantile([r['bands_m2'] for r in out],[.1,.5,.9],axis=0).tolist(),band_edges_per_m=edges.tolist(),valid_modes=counts,window_statistics=out)
(p/'source-spectral-65.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n');print(summary['rms_p0_p10_p50_p90_p100'],summary['bandpower_p10_p50_p90_m2'])
