"""Frozen original terrain for one method comparison; not a real-world DEM."""
from pathlib import Path
import hashlib,json,time
import numpy as np
p=Path(__file__).resolve().parent
SEED=20261225; N=256; SIDE=8000.; RELIEF=400.
# wavelength (m), orientation degrees, amplitude m, all authors' values.
MODES=((5100.,18.,90.),(3850.,-39.,63.),(3100.,69.,55.),
       (2450.,-17.,35.),(1900.,42.,19.),(1550.,-71.,12.),
       (1180.,11.,5.),(980.,58.,3.))
def make(seed):
    rng=np.random.default_rng(seed)
    v=np.linspace(0.,SIDE,N);x,y=np.meshgrid(v,v)
    h=150.*y/SIDE+30.*x/SIDE
    phases=rng.uniform(0.,2*np.pi,len(MODES))
    for (wavelength,az,amp),phase in zip(MODES,phases,strict=True):
        t=np.deg2rad(az)
        h+=amp*np.cos(2*np.pi*(np.cos(t)*x+np.sin(t)*y)/wavelength+phase)
    h=(h-h.min())*(RELIEF/(h.max()-h.min()))
    return np.ascontiguousarray(h,dtype='<f8'),phases
if __name__=='__main__':
    st=time.perf_counter();a,ph=make(SEED);b,_=make(SEED)
    assert a.tobytes()==b.tobytes() and np.isfinite(a).all()
    out=p/'H0.npy';assert not out.exists()
    np.save(out,a,allow_pickle=False)
    hashfile=hashlib.sha256(out.read_bytes()).hexdigest()
    report=dict(seed=SEED,n=N,width_m=SIDE,relief_m=RELIEF,cell_step_m=SIDE/(N-1),
                modes=MODES,phases=ph.tolist(),minimum=float(a.min()),maximum=float(a.max()),
                mean=float(a.mean()),file_sha256=hashfile,data_sha256=hashlib.sha256(a.tobytes()).hexdigest(),
                repeat_exact=True,wall_s=time.perf_counter()-st)
    (p/'H0.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report))
