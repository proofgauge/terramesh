"""Read-only diagnostic: no original solver/diagnostics or 3D render."""
from pathlib import Path
import numpy as np, json, hashlib
p=Path('terramesh-w8-wide-watersheds-private-20261225');N=257;n=N*N
names=['coarse-final.bin','fine-final.bin','global-graphs.json']
for typ in ['D8','PL']:
 names += [f'fine-f32-{typ}-raw-{s}.i32' for s in ('receiver','strahler025')]
hashes={name:hashlib.sha256((p/name).read_bytes()).hexdigest() for name in names}
a=np.fromfile(p/'coarse-final.bin',dtype='<f8').reshape(N,N);b=np.fromfile(p/'fine-final.bin',dtype='<f8').reshape(N,N);assert a.shape==b.shape==(N,N) and np.isfinite(a).all() and np.isfinite(b).all()
d=np.abs(a-b);idx=np.arange(n);r,c=idx//N,idx%N;maxidx=np.unravel_index(d.argmax(),d.shape);windows=[(name,i,j) for name,i,j in [('center',96,96),('south',32,96),('north',160,96),('west',96,32),('east',96,160)]]
result={'scope':'Stored arrays only; inclusive both-node counts not five-arm strict central proof; no render, no gate change', 'hashes':hashes,'global':{'rms_m':float(np.sqrt(np.mean(d*d))), 'max_m':float(d.max()),'max_location':[int(x) for x in maxidx],'n_gt10':int(np.count_nonzero(d>10)),'hard_hold':bool(d.max()>10)},'crop':{},'graph':{}}
for name,i,j in windows:
 q=d[i:i+65,j:j+65]; result['crop'][name]={'rms_m':float(np.sqrt(np.mean(q*q))), 'max_m':float(q.max()), 'n_gt10':int(np.count_nonzero(q>10))}
for typ in ['D8','PL']:
 pre=f'fine-f32-{typ}-raw'; recv=np.fromfile(p/f'{pre}-receiver.i32',dtype='<i4'); order=np.fromfile(p/f'{pre}-strahler025.i32',dtype='<i4');assert recv.shape==order.shape==(n,);assert (recv>=-1).all() and (recv<n).all() and (order>=0).all()
 valid=(recv>=0)&(order>0);js=recv[valid];ii=idx[valid];good=order[js]>0;js=js[good];ii=ii[good]; counts=np.bincount(js,minlength=n)
 info=result['graph'][typ]={'global_active_edges':int(len(ii)),'global_incoming_ge2':int(np.count_nonzero(counts>=2)),'global_max_strahler':int(order.max()),'windows':{}}
 for name,i,j in windows:
  mask=(r>=i)&(r<=i+64)&(c>=j)&(c<=j+64);both=mask[ii]&mask[js]; count=np.bincount(js[both],minlength=n);info['windows'][name]={'inclusive_internal_active_edges':int(both.sum()),'inclusive_incoming_ge2':int(np.count_nonzero(count>=2)),'in_window_max_strahler':int(order[mask].max())}
Path('terramesh-w8-root-readback-20261225/evidence.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
