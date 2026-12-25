"""Aggregated power statistics only; source phases are never saved or copied."""
from pathlib import Path
import json,numpy as np
p=Path(__file__).resolve().parent;d=8000/255.;edges=np.array([0,1/8000,1/4000,1/2000,1/1000,1/500,1/250,1/125,1/62.745098,1.0])
out={}
for name in ('central','south-holdout','north-holdout'):
 h=np.load(p/(name+'-256.npy'),allow_pickle=False).astype(float);n=len(h);Y,X=np.meshgrid((np.arange(n)-(n-1)/2)*d,(np.arange(n)-(n-1)/2)*d,indexing='ij')
 A=np.stack((np.ones(n*n),X.ravel(),Y.ravel()),1);coef=np.linalg.lstsq(A,h.ravel(),rcond=None)[0];res=h-(A@coef).reshape(n,n)
 win=np.hanning(n);w=win[:,None]*win[None,:];z=res*w;f=np.fft.fft2(z);pow=abs(f)**2/(n*n*np.sum(w*w))
 xx,yy=np.meshgrid(np.fft.fftfreq(n,d),np.fft.fftfreq(n,d));freq=np.hypot(xx,yy)
 buckets=[]
 for a,b in zip(edges[:-1],edges[1:]):
  m=(freq>=a)&(freq<b)&(freq>0)
  buckets.append(dict(freq_per_m=[float(a),float(b)],variance_m2=float(pow[m].sum()),modes=int(m.sum())))
 out[name]=dict(planar_slope_xy=coef[1:].tolist(),detrended_height_RMS=float(res.std()),windowed_RMS=float(np.sqrt(pow.sum())),bands=buckets)
(p/'spectral-statistics.json').write_text(json.dumps(out,indent=2));print([(k,round(v['detrended_height_RMS'],2),[round(b['variance_m2'],1) for b in v['bands']]) for k,v in out.items()])
