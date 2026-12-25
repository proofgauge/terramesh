"""Original erosion as a negative control on common generated H0, unchanged algorithm."""
from pathlib import Path
import time,sys,json,hashlib,resource,numpy as np
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parents[1]/'src'))
from terramesh.generator import _hydraulic_erosion
source=p/'H0.npy'
assert hashlib.sha256(source.read_bytes()).hexdigest()=='10db77ba6c0984b5837512416946a5681e09de9df88e08291b0544f8f4202792'
h=np.load(source,allow_pickle=False);assert h.shape==(256,256)
def compute():
    a,flow=_hydraulic_erosion(h/400.,.38,24,np.random.default_rng(20261225))
    return np.asarray(a,dtype='<f8')*400.,flow
t=time.perf_counter();a,flow=compute();elapsed=time.perf_counter()-t;b,f2=compute()
assert np.isfinite(a).all() and np.array_equal(a,b) and np.array_equal(flow,f2)
out=p/'T0';out.mkdir(exist_ok=False)
np.save(out/'H0_legacy.npy',a,allow_pickle=False)
delta=a-h;area=(8000/255)**2
result=dict(method='legacy unchanged normalized hydraulic + thermal erosion, negative control',
    input_SHA256=hashlib.sha256(source.read_bytes()).hexdigest(),
    output_SHA256=hashlib.sha256((out/'H0_legacy.npy').read_bytes()).hexdigest(),seed=20261225,
    strength=.38,iterations=24,repeat_exact=True,wall_s=elapsed,
    maxrss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    minimum_m=float(a.min()),maximum_m=float(a.max()),rms_change_m=float(np.sqrt(np.mean(delta**2))),
    net_height_volume_delta_m3=float(delta.sum()*area),relative_integral_change=float(delta.sum()/h.sum()),
    mass_budget_pass=False,note='existing method renormalizes relief, removes material and uses wrapped thermal neighbors; not a conservation claim')
(out/'evidence.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
