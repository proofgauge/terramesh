"""Previously fixed source windows: central calibration scalar, held-out aggregate. No geometry returned."""
from pathlib import Path
import numpy as np,hashlib,json
p=Path(__file__).resolve().parent;b=p.parent;src=b/'terramesh-judea-dem-reference-private-20261225';s=b/'terramesh-w4-nonperiodic-ribbons-private-20261225'/'source-spectral-65.json';sha=lambda x:hashlib.sha256(x.read_bytes()).hexdigest();assert sha(s)=='19e894b9f9cfb80a09d13afa1c077934f8b311b1dc74bb7d7a67a6b1497b152a';data=json.loads(s.read_text());D=8000/255.;N=65;Y,X=np.meshgrid((np.arange(N)-32)*D,(np.arange(N)-32)*D,indexing='ij');A=np.stack([np.ones(N*N),X.ravel(),Y.ravel()],1);out=[]
for name in ('central','south-holdout','north-holdout'):
 path=src/(name+'-256.npy');h=np.load(path,allow_pickle=False).astype(float)
 for i in (0,95,191):
  for j in (0,95,191):
   q=np.linalg.lstsq(A,h[i:i+65,j:j+65].ravel(),rcond=None)[0];out.append(dict(region=name,row=i,col=j,source_sha256=sha(path),plane_magnitude=float(np.hypot(q[1],q[2])),plane_span_m=float((abs(q[1])+abs(q[2]))*64*D)))
train=[w for w in out if w['region']=='central'];rtrain=[w['rms'] for w in data['window_statistics'] if w['region']=='central'];hold=[w for w in out if w['region']!='central'];rh=[w['rms'] for w in data['window_statistics'] if w['region']!='central'];q=lambda x:np.quantile(x,[.1,.5,.9]).tolist();res=dict(source_only=True,source_spectral_sha256=sha(s),training_windows=9,training_RMS_median_m=float(np.median(rtrain)),training_plane_span_median_m=float(np.median([w['plane_span_m'] for w in train])),training_rms_q=q(rtrain),training_plane_span_q=q([w['plane_span_m'] for w in train]),holdout_windows=18,holdout_rms_q=q(rh),holdout_plane_span_q=q([w['plane_span_m'] for w in hold]),holdout_previously_seen_aggregate=True,window_only_scalar_stats=out)
(p/'training-source.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n');print({k:v for k,v in res.items() if k!='window_only_scalar_stats'})
