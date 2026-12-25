from pathlib import Path
import json,numpy as np
p=Path(__file__).resolve().parent;src=p.parent/'terramesh-judea-dem-reference-private-20261225';d=8000/255.;edges=np.array([0,1/8000,1/4000,1/2000,1/1000,1/500,1/250,1/125,1/62.745098,1.0])
out=[]
for name in ('central','south-holdout','north-holdout'):
 h0=np.load(src/(name+'-256.npy'),allow_pickle=False).astype(float)
 for u in (0,159):
  for v in (0,159):
   h=h0[u:u+97,v:v+97];n=len(h);Y,X=np.meshgrid((np.arange(n)-(n-1)/2)*d,(np.arange(n)-(n-1)/2)*d,indexing='ij')
   A=np.stack((np.ones(n*n),X.ravel(),Y.ravel()),1);coef=np.linalg.lstsq(A,h.ravel(),rcond=None)[0];res=h-(A@coef).reshape(n,n)
   win=np.hanning(n);w=win[:,None]*win[None,:];z=res*w;f=np.fft.fft2(z);power=abs(f)**2/(n*n*np.sum(w*w))
   xx,yy=np.meshgrid(np.fft.fftfreq(n,d),np.fft.fftfreq(n,d));freq=np.hypot(xx,yy)
   bands=[];counts=[]
   for a,b in zip(edges[:-1],edges[1:]):
    m=(freq>=a)&(freq<b)&(freq>0);bands.append(float(power[m].sum()));counts.append(int(m.sum()))
   assert sum(counts)==n*n-1
   out.append(dict(region=name,row=u,col=v,rms=float(res.std()),bands_m2=bands,valid_modes=counts))
summary={'rms_p0_p10_p50_p90_p100':np.quantile([r['rms'] for r in out],[0,.1,.5,.9,1]).tolist(),'bandpower_p10_p50_p90_m2':np.quantile([r['bands_m2'] for r in out],[.1,.5,.9],axis=0).tolist(),'band_edges_per_m':edges.tolist(),'valid_modes':out[0]['valid_modes'],'window_statistics':out}
(p/'spectral-evidence.json').write_text(json.dumps(summary,indent=2)+'\n')
print(summary['rms_p0_p10_p50_p90_p100'],summary['valid_modes'],summary['bandpower_p10_p50_p90_m2'])
