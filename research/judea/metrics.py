"""Independent actual heightfield metrics; raw D8 route, no filled surface."""
from pathlib import Path
import argparse,hashlib,json,time,numpy as np
N=256; DX=8000./255.
def raw_d8(h):
    n=h.shape[0];index=np.arange(n*n).reshape(n,n)
    best=np.zeros((n,n));dst=np.full((n,n),-1,np.int64)
    # Eight deterministic non-periodic neighbors; ties resolved by declared order.
    for di,dj in ((-1,0),(0,-1),(0,1),(1,0),(-1,-1),(-1,1),(1,-1),(1,1)):
        i=slice(max(0,-di),min(n,n-di));j=slice(max(0,-dj),min(n,n-dj))
        ii=slice(max(0,di),min(n,n+di));jj=slice(max(0,dj),min(n,n+dj))
        slope=(h[i,j]-h[ii,jj])/(DX*np.hypot(di,dj))
        mask=slope>best[i,j];best[i,j][mask]=slope[mask];dst[i,j][mask]=index[ii,jj][mask]
    edge=np.zeros((n,n),bool);edge[[0,-1],:]=True;edge[:,[0,-1]]=True;dst[edge]=-1
    f=dst.ravel();hh=h.ravel();order=np.argsort(hh,kind='stable')
    flags=edge.ravel().copy()
    for i in order:
        if f[i]>=0:
            assert hh[f[i]]<hh[i]
            flags[i]=flags[f[i]]
    w=np.ones(n);w[[0,-1]]=.5;area=(w[:,None]*w[None,:]).ravel()*DX**2
    flow=area.copy()
    for i in order[::-1]:
        if f[i]>=0:flow[f[i]]+=flow[i]
    assert abs(flow[f<0].sum()-area.sum())/area.sum()<1e-12
    deg=np.bincount(f[f>=0],minlength=n*n)
    return dict(outlet_connected_cell_fraction=float(flags.mean()),outlet_connected_area_fraction=float(area[flags].sum()/area.sum()),interior_pit_count=int(np.count_nonzero((f<0)&~edge.ravel())),branch_count=int(np.count_nonzero(deg>=2)),outlet_flow_total_m2=float(flow[edge.ravel()].sum()),terminal_pit_flow_total_m2=float(flow[(f<0)&~edge.ravel()].sum()),all_surface_area_m2=float(area.sum()),max_accumulation_m2=float(flow.max()))
def evaluate(h,h0):
    assert h.shape==(N,N) and np.isfinite(h).all()
    grad=np.gradient(h,DX,edge_order=2)
    slope=np.degrees(np.arctan(np.hypot(*grad)))
    w=np.ones(N);w[[0,-1]]=.5;area=w[:,None]*w[None,:]*DX**2
    dif=h-h0;v=float(np.sum(h*area));v0=float(np.sum(h0*area))
    result=dict(relief_m=float(np.ptp(h)),height_p10_p50_p90_m=np.quantile(h,[.1,.5,.9]).tolist(),slope_deg_p10_p50_p90_p99_max=np.quantile(slope,[.1,.5,.9,.99,1]).tolist(),storage_m3=v,delta_storage_m3=v-v0,
                relative_storage_change=(v-v0)/v0,rms_change_m=float(np.sqrt(np.mean(dif*dif))),
                maximum_abs_change_m=float(np.abs(dif).max()),data_sha256=hashlib.sha256(np.asarray(h,dtype='<f8').tobytes()).hexdigest())
    result.update(raw_d8(h));return result
if __name__=='__main__':
    p=Path(__file__).resolve().parent
    ap=argparse.ArgumentParser();ap.add_argument('--input',action='append',required=True);ap.add_argument('--output',type=Path,required=True)
    args=ap.parse_args();assert not args.output.exists()
    h0=np.load(p/'H0.npy',allow_pickle=False);rr={}
    st=time.perf_counter()
    for line in args.input:
        name,fn=line.split('=',1);h=np.load(Path(fn),allow_pickle=False);rr[name]=evaluate(h,h0)
    report=dict(results=rr,wall_s=time.perf_counter()-st,raw_downhill_strict_no_priority_fill=True,units='meters and degrees, dual-cell plan area')
    args.output.write_text(json.dumps(report,indent=2));print(json.dumps(report))
